function [RestData, EventData, RestingBaselines, basefile] = EnsureStageThreeVarsLoaded( ...
    animalID, RestData, EventData, RestingBaselines, basefile)
% EnsureStageThreeVarsLoaded
% Make sure RestData, EventData, and RestingBaselines exist. If any is
% empty/missing, try to load it from disk. Errors clearly if not found.
%
% USAGE (before step 8 in your StageThree):
%   if ~exist('basefile','var') || isempty(basefile)
%       basefile = [animalID '_RestingBaselines.mat'];
%   end
%   if ~exist('RestData','var'); RestData = []; end
%   if ~exist('EventData','var'); EventData = []; end
%   if ~exist('RestingBaselines','var'); RestingBaselines = []; end
%   [RestData, EventData, RestingBaselines, basefile] = EnsureStageThreeVarsLoaded( ...
%       animalID, RestData, EventData, RestingBaselines, basefile);
%
% INPUTS
%   animalID          : Required to resolve default filenames.
%   RestData          : [] or existing struct (kept if non-empty)
%   EventData         : [] or existing struct (kept if non-empty)
%   RestingBaselines  : [] or existing struct (kept if non-empty)
%   basefile          : [] or '[animal]_RestingBaselines.mat'
%
% OUTPUTS
%   RestData, EventData, RestingBaselines : ensured in workspace
%   basefile                              : resolved path for baselines

    if nargin < 1 || isempty(animalID)
        error('StageThree:MissingAnimalID', ...
              'Variable "animalID" is required to resolve file names.');
    end

    if nargin < 5 || isempty(basefile)
        basefile = [animalID '_RestingBaselines.mat'];
    end
    if nargin < 2 || isempty(RestData);         RestData = [];         end
    if nargin < 3 || isempty(EventData);        EventData = [];        end
    if nargin < 4 || isempty(RestingBaselines); RestingBaselines = []; end

    % --- RestData ---
    if isempty(RestData)
        rdFile = [animalID '_RestData.mat'];
        if ~isfile(rdFile)
            d = dir('*_RestData.mat');
            if numel(d) == 1
                rdFile = d(1).name;
            elseif numel(d) > 1
                error('StageThree:AmbiguousRestData', ...
                      'Multiple *_RestData.mat files found. Keep only the correct one or load RestData yourself.');
            else
                error('StageThree:MissingRestData', ...
                      'No RestData in memory and no *_RestData.mat file found.');
            end
        end
        RestData = loadRequiredVar(rdFile, 'RestData');
    end

    % --- EventData ---
    if isempty(EventData)
        evFile = [animalID '_EventData.mat'];
        if ~isfile(evFile)
            d = dir('*_EventData.mat');
            if numel(d) == 1
                evFile = d(1).name;
            elseif numel(d) > 1
                error('StageThree:AmbiguousEventData', ...
                      'Multiple *_EventData.mat files found. Keep only the correct one or load EventData yourself.');
            else
                error('StageThree:MissingEventData', ...
                      'No EventData in memory and no *_EventData.mat file found.');
            end
        end
        EventData = loadRequiredVar(evFile, 'EventData');
    end

    % --- RestingBaselines ---
    if isempty(RestingBaselines)
        rbFile = basefile;
        if ~isfile(rbFile)
            d = dir('*_RestingBaselines.mat');
            if numel(d) == 1
                rbFile = d(1).name;
            elseif numel(d) > 1
                error('StageThree:AmbiguousBaselines', ...
                      'Multiple *_RestingBaselines.mat files found. Keep only the correct one or load RestingBaselines yourself.');
            else
                error('StageThree:MissingBaselines', ...
                      'No RestingBaselines in memory and no *_RestingBaselines.mat file found.');
            end
        end
        RestingBaselines = loadRequiredVar(rbFile, 'RestingBaselines');
        basefile = rbFile; % keep the resolved path/name
    end
end

% ========================== helpers ==========================
function outVar = loadRequiredVar(matFile, varName)
    if ~isfile(matFile)
        error('StageThree:MissingFile', 'Required file not found: %s', matFile);
    end
    S = load(matFile, varName);
    if ~isfield(S, varName)
        error('StageThree:MissingVarInFile', 'Variable "%s" not found in file: %s', varName, matFile);
    end
    outVar = S.(varName);
end
