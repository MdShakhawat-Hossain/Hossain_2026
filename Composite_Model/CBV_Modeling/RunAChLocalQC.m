function RunAChLocalQC()
% LOCAL ACh QUALITY REVIEW — no modeling, no exclusions, no data uploads.
% Set cfg.inputFolder and optionally cfg.fieldPath / cfg.filePattern below.
% First run with cfg.mode='inventory'; inspect ACh_CandidateInventory.csv.
% Then set cfg.mode='plots', optionally specify cfg.fieldPath.
%
% Handles numeric time series, event-trial matrices, and nested MAT structs.
% Never writes to source data or modifies existing exclusion lists.

cfg.inputFolder = 'D:\NEACh';            % CHANGE if your exports live elsewhere
cfg.outputFolder = 'D:\ACh_Local_QC';
cfg.filePattern = '*.mat';               % Can narrow to '*full.mat', etc.
cfg.mode = 'inventory';                  % 'inventory' then 'plots'
cfg.fieldPath = '';                      % e.g. PopEventStats.panels.Contra.GFP_ACh.raw
cfg.timeFieldPath = '';                  % optional; otherwise index / 30 Hz
cfg.fs = 30;                            % fallback ONLY if time unavailable
cfg.maxFileMB = 1000;                   % skip large files, with inventory notice
cfg.maxDepth = 7;
cfg.maxPlots = inf;
cfg.trialsPerFigure = 40;
cfg.secondsPerZoom = 180;
cfg.decimationLimit = 12000;
cfg.minSamples = 30;
cfg.includeSubfolders = true;
cfg.writePNG = true;

AChLocalQC(cfg);
end
