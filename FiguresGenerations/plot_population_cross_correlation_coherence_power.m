%%
clear
clc; close all;
% Animal IDs
FP_animalIDs = {'NEACh059','NEACh065','NEACh066'}; 
% FP_animalIDs = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'}; 
%% make sure the code repository and data are present in the current directory
currentFolder = pwd;
addpath(genpath(currentFolder));
fileparts = strsplit(currentFolder,filesep);
if ismac
    rootFolder = fullfile(filesep,fileparts{1:end});
    delim = '/';
else
    rootFolder = fullfile(fileparts{1:end});
    delim = '\';
end
%% If you want *all animals* found in each file:
PlotPopulationCoherence(rootFolder, []);                 % defaults: exclude Rest, weight by N
PlotPopulationCrossCorrelation(rootFolder, []);          % defaults: weight by N
PlotPopulationWelchPower(rootFolder, []);                % defaults: weight by N

%% Or specify animals explicitly and tweak options:
% PlotPopulationCoherence(rootFolder, {'M1','M2','M3'}, 'includeRest', true, 'weightByTrials', false);
