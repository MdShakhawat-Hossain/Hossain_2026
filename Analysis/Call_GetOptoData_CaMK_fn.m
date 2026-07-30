clc; clear all; close all;
load AnalysisResults_CaMKIIa.mat
mice = {'NEACh056','NEACh059','NEACh065','NEACh066'};
% If you want specific categories, pass them; otherwise it auto-discovers:
cats = {'PreActive','PreInactive','InactiveToActive','Inactive','AllOptostim'};
optoData_CaMK = GetOptoData_CaMK_fn(AnalysisResults, mice, cats);
save('optoData_CaMK.mat', 'optoData_CaMK');

load AnalysisResults_OptoNE.mat
NE_mice   = {'NEACh074'};
cats = {'PreActive','PreInactive','InactiveToActive','Inactive'};
optoData_NE= GetOptoData_NE_fn(AnalysisResults, NE_mice, cats);
save optoData_NE.mat optoData_NE


% save optoData_camk.mat optoData

%% Copy NE fields from optoData_NE into optoData_CaMK (per category)
clear; clc;

% Load both structures (assumes variable is named 'optoData' inside each .mat)
load('optoData_CaMK.mat');   camk = optoData_CaMK;   % target
load('optoData_NE.mat');     ne   = optoData_NE;   % source

categories     = {'PreActive','PreInactive','InactiveToActive','Inactive'};
fieldsToCopy   = {'NE','NE_mean','NE_CI95_half'};

for i = 1:numel(categories)
    cat = categories{i};

    if ~isfield(ne, cat)
        fprintf('[WARN] Missing category in NE: %s\n', cat);
        continue;
    end
    if ~isfield(camk, cat) || isempty(camk.(cat))
        camk.(cat) = struct();  % make sure target category exists
    end

    for k = 1:numel(fieldsToCopy)
        f = fieldsToCopy{k};
        if isfield(ne.(cat), f)
            camk.(cat).(f) = ne.(cat).(f);   % overwrite/insert
            fprintf('[OK] %s.%s copied.\n', cat, f);
        else
            fprintf('[MISS] %s.%s not found in NE, skipped.\n', cat, f);
        end
    end
end

% Save to a new file to keep the original intact
optoData = camk; %#ok<NASGU>
save('optoData_CaMK_withNE.mat','optoData');
fprintf('\nSaved: optoData_CaMK_withNE.mat\n');