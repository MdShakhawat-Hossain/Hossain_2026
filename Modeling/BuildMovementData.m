%% =========================================================================
% Build and save combined movement-event data
%
% Inputs:
%   1) movement_PopulationMeanCI_All.mat
%   2) movement_PopulationMeanCI_All_NEACh.mat
%
% Expected source location:
%   PopEventStats.panels.Movement_2p5_to_5
%
% IMPORTANT FIELD RULES:
%   - CaMK is taken from fileCaMK  -> panel.GFP_NE.mean
%   - NE   is taken from fileNEACh -> panel.GFP_NE.mean
%   - ACh  is taken from fileNEACh -> panel.GFP_ACh.mean
%   - CBV raw traces are combined from both files -> panel.CBV_Combined.(cbvField)
%
% Output:
%   MovementData_Combined_Movement2p5to5.mat
%
% Saved struct:
%   MovementData.movement_2p5_to_5
%
% Fields:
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
% Optional segmented versions:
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
fileCaMK  = fullfile('movement_PopulationMeanCI_All.mat');
fileNEACh = fullfile('movement_PopulationMeanCI_All_NEACh.mat');

panelName = 'Movement_2p5_to_5';

% Which CBV traces to use for recomputing combined CBV
%   'rawUsed' = filtered traces actually used for saved mean/CI
%   'raw'     = original unfiltered traces
cbvField = 'rawUsed';
% cbvField = 'raw';

% Output file
outFile = 'MovementData_Combined_Movement2p5to5.mat';

% Optional segment to save as well
fs = 30;
time_segment = ((0*fs)+1):(13*fs);

%% ---------------- checks ----------------
if ~isfile(fileCaMK)
    error('%s not found.', fileCaMK);
end
if ~isfile(fileNEACh)
    error('%s not found.', fileNEACh);
end

%% ---------------- load source files ----------------
S1 = load(fileCaMK,'PopEventStats');
S2 = load(fileNEACh,'PopEventStats');

if ~isfield(S1,'PopEventStats')
    error('PopEventStats not found in %s.', fileCaMK);
end
if ~isfield(S2,'PopEventStats')
    error('PopEventStats not found in %s.', fileNEACh);
end

PopEventStats_CaMK  = S1.PopEventStats;
PopEventStats_NEACh = S2.PopEventStats;

if ~isfield(PopEventStats_CaMK,'panels') || ~isfield(PopEventStats_CaMK.panels,panelName)
    error('PopEventStats.panels.%s not found in %s.', panelName, fileCaMK);
end
if ~isfield(PopEventStats_NEACh,'panels') || ~isfield(PopEventStats_NEACh.panels,panelName)
    error('PopEventStats.panels.%s not found in %s.', panelName, fileNEACh);
end

panelCaMK  = PopEventStats_CaMK.panels.(panelName);
panelNEACh = PopEventStats_NEACh.panels.(panelName);

%% ---------------- initialize output ----------------
MovementData = struct();
MovementData.info = struct();
MovementData.info.sourceFile_CaMK  = fileCaMK;
MovementData.info.sourceFile_NEACh = fileNEACh;
MovementData.info.panelName        = panelName;
MovementData.info.cbvFieldUsed     = cbvField;
MovementData.info.fs               = fs;
MovementData.info.time_segment     = time_segment;
MovementData.info.createdBy        = mfilename;

MovementData.movement_2p5_to_5 = struct();

%% ---------------- time ----------------
t = [];
if isfield(panelCaMK,'time') && ~isempty(panelCaMK.time)
    t = panelCaMK.time(:);
elseif isfield(panelNEACh,'time') && ~isempty(panelNEACh.time)
    t = panelNEACh.time(:);
elseif isfield(PopEventStats_CaMK,'time') && ~isempty(PopEventStats_CaMK.time)
    t = PopEventStats_CaMK.time(:);
elseif isfield(PopEventStats_NEACh,'time') && ~isempty(PopEventStats_NEACh.time)
    t = PopEventStats_NEACh.time(:);
end
MovementData.movement_2p5_to_5.time = t;

%% ---------------- CaMK from CaMK file: panel.GFP_NE.mean ----------------
CaMK = [];
if isfield(panelCaMK,'GFP_NE') && isfield(panelCaMK.GFP_NE,'mean') && ~isempty(panelCaMK.GFP_NE.mean)
    CaMK = panelCaMK.GFP_NE.mean(:);
else
    error('Could not find CaMK trace at PopEventStats.panels.%s.GFP_NE.mean in %s.', panelName, fileCaMK);
end
MovementData.movement_2p5_to_5.CaMK = CaMK;

%% ---------------- NE from NEACh file: panel.GFP_NE.mean ----------------
NE = [];
if isfield(panelNEACh,'GFP_NE') && isfield(panelNEACh.GFP_NE,'mean') && ~isempty(panelNEACh.GFP_NE.mean)
    NE = panelNEACh.GFP_NE.mean(:);
else
    error('Could not find NE trace at PopEventStats.panels.%s.GFP_NE.mean in %s.', panelName, fileNEACh);
end
MovementData.movement_2p5_to_5.NE = NE;

%% ---------------- ACh from NEACh file: panel.GFP_ACh.mean ----------------
ACh = [];
if isfield(panelNEACh,'GFP_ACh') && isfield(panelNEACh.GFP_ACh,'mean') && ~isempty(panelNEACh.GFP_ACh.mean)
    ACh = panelNEACh.GFP_ACh.mean(:);
else
    error('Could not find ACh trace at PopEventStats.panels.%s.GFP_ACh.mean in %s.', panelName, fileNEACh);
end
MovementData.movement_2p5_to_5.ACh = ACh;

%% ---------------- CBV raw traces from both files ----------------
CBV1_raw = [];
CBV2_raw = [];

if isfield(panelCaMK,'CBV_Combined') && isfield(panelCaMK.CBV_Combined,cbvField)
    CBV1_raw = panelCaMK.CBV_Combined.(cbvField);
else
    error('Could not find panel.CBV_Combined.%s in %s.', cbvField, fileCaMK);
end

if isfield(panelNEACh,'CBV_Combined') && isfield(panelNEACh.CBV_Combined,cbvField)
    CBV2_raw = panelNEACh.CBV_Combined.(cbvField);
else
    error('Could not find panel.CBV_Combined.%s in %s.', cbvField, fileNEACh);
end

%% ---------------- combine CBV and recompute stats ----------------
if isempty(CBV1_raw) && isempty(CBV2_raw)
    CBV_all       = [];
    CBV_mean      = [];
    CBV_ci95      = [];
    CBV_ci95_full = [];
    CBV_N         = [];
else
    if isempty(CBV1_raw)
        CBV_all = CBV2_raw;
    elseif isempty(CBV2_raw)
        CBV_all = CBV1_raw;
    else
        if size(CBV1_raw,2) ~= size(CBV2_raw,2)
            error('CBV trace length mismatch: %d vs %d', ...
                size(CBV1_raw,2), size(CBV2_raw,2));
        end
        CBV_all = [CBV1_raw; CBV2_raw];
    end

    CBV_N    = sum(~isnan(CBV_all),1);
    CBV_mean = mean(CBV_all,1,'omitnan');
    CBV_std  = std(CBV_all,0,1,'omitnan');
    CBV_sem  = CBV_std ./ sqrt(max(CBV_N,1));

    tcrit = tinv(0.975, max(CBV_N - 1, 1));
    tcrit(CBV_N < 2) = NaN;

    CBV_ci95      = tcrit .* CBV_sem;      % positive half-width
    CBV_ci95_full = [-CBV_ci95; CBV_ci95];
end

MovementData.movement_2p5_to_5.CBV              = CBV_mean(:);
MovementData.movement_2p5_to_5.CBV_CI95         = CBV_ci95(:);
MovementData.movement_2p5_to_5.CBV_CI95_full    = CBV_ci95_full;
MovementData.movement_2p5_to_5.CBV_N            = CBV_N(:);
MovementData.movement_2p5_to_5.CBV_raw_combined = CBV_all;

%% ---------------- optional segmented versions ----------------
MovementData.movement_2p5_to_5.time_seg          = safeIndexVec(t, time_segment);
MovementData.movement_2p5_to_5.CaMK_seg          = safeIndexVec(CaMK, time_segment);
MovementData.movement_2p5_to_5.NE_seg            = safeIndexVec(NE, time_segment);
MovementData.movement_2p5_to_5.ACh_seg           = safeIndexVec(ACh, time_segment);
MovementData.movement_2p5_to_5.CBV_seg           = safeIndexVec(CBV_mean(:), time_segment);
MovementData.movement_2p5_to_5.CBV_CI95_seg      = safeIndexVec(CBV_ci95(:), time_segment);
MovementData.movement_2p5_to_5.CBV_N_seg         = safeIndexVec(CBV_N(:), time_segment);

if ~isempty(CBV_ci95_full) && size(CBV_ci95_full,2) >= max(time_segment)
    MovementData.movement_2p5_to_5.CBV_CI95_full_seg = CBV_ci95_full(:,time_segment);
else
    MovementData.movement_2p5_to_5.CBV_CI95_full_seg = [];
end

%% ---------------- save ----------------
save(outFile,'MovementData','-v7.3');
fprintf('Saved %s\n', outFile);

%% ---------------- example load/use ----------------
% load('MovementData_Combined_Movement2p5to5.mat','MovementData')
% x    = MovementData.movement_2p5_to_5.CBV;
% ci   = MovementData.movement_2p5_to_5.CBV_CI95;
% ne   = MovementData.movement_2p5_to_5.NE;
% ach  = MovementData.movement_2p5_to_5.ACh;
% camk = MovementData.movement_2p5_to_5.CaMK;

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