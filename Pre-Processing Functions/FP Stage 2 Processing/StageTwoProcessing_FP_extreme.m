function StageTwoProcessing_FP_extreme()
% STAGETWOPROCESSING_FP_GRABNE  Stage-2 processing pipeline for GRAB-NE/GRAB-ACh fiber photometry experiments.
%
%   STAGETWOPROCESSING_FP_GRABNE() runs the second-stage analysis pipeline for
%   experiments combining TDT fiber photometry and LabVIEW analog acquisition.
%   The function is intended to be executed from a directory containing the
%   session's *_RawData.mat and *_FiberData.mat files.
%
%   The pipeline performs the following blocks, in order:
%
%   BLOCK [0]  Workspace setup and file discovery
%       - Identifies all *_RawData.mat files in the current directory
%       - Extracts animal and file metadata
%
%   BLOCK [1]  TDT fiber photometry processing
%       - Prompts the user to select an analysis type:
%           'y' : percent-change dF/F analysis (with user-defined trimming)
%           'n' : skip fiber processing (still requires trim time)
%       - Calls the appropriate TDT fiber processing function
%
%   BLOCK [2]  DeepLabCut pupil tracking processing
%       - Processes DLC CSV files for pupil diameter tracking
%       - Integrates pupil measurements for downstream analysis
%
%   BLOCK [3]  LabVIEW–TDT time synchronization
%       - Aligns LabVIEW and TDT data streams using duplicated force/pressure sensors
%       - Uses cross-correlation on a manually selected sync window
%       - Advances LabVIEW data by the detected offset
%       - Writes aligned TDT photometry data into RawData structures
%
%   BLOCK [4]  RawData → ProcData conversion
%       - Generates ProcData structures from aligned RawData files
%       - Processes neural bands, whisker and force signals, EMG power, and pupil data
%       - Creates or updates behavioral thresholds as needed
%
%   REQUIRED FILES (must be in the current directory):
%       *_RawData.mat
%       *_FiberData.mat
%       DeepLabCut pupil tracking CSV files
%
%   REQUIRED FUNCTIONS (must be on MATLAB path):
%       GetFileInfo_FP
%       TDTFiberPhotometry_bilateralGRABNE_Percent
%       DLCPupilTrack_Processing_8point
%       TemplateMatchFiberData_FP_Optimized
%       ProcessRawDataFiles_FP_GRABNE
%
%   OUTPUTS:
%       - Updated *_RawData.mat files with aligned TDT and LabVIEW signals
%       - *_ProcData.mat files containing processed neural and behavioral data
%       - Synchronization verification figures saved under Figures/XCorr Shift/
%
%   USAGE:
%       cd <session_directory>
%       StageTwoProcessing_FP_GRABNE
%
%   NOTES:
%       - This function is interactive and requires user input.
%       - Manual sync window selection is recommended for reliable alignment.
%       - The script assumes that RawData.notes contains valid sampling rates
%         and trial duration fields required by downstream processing.
%% BLOCK PURPOSE: [0] Load the script's necessary variables and data structures.
clc; clear all; close all
disp('Analyzing Block [0] Preparing the workspace and loading variables.'); disp(' ')
% Character list of all RawData files
rawDataFileStruct = dir('*_RawData.mat');
rawDataFiles = {rawDataFileStruct.name}';
rawDataFileIDs = char(rawDataFiles);
[animalID,~,~] = GetFileInfo_FP(rawDataFileIDs(1,:));
curDir = cd;
dirBreaks = strfind(curDir,'\');
curFolder = curDir(dirBreaks(end) + 1:end);

%% BLOCK PURPOSE: [1] Fiber Photometry data
disp('Analyzing Block [1] Processing TDT fiber photometry data.'); disp(' ')
% generate locations for fiberData
filelocation = pwd;

% run the fiber data analysis
codeVersion = input('Do you want to run the fiber photometry analysis from start (y or n): ','s'); disp(' '); % select which analysis to run

    if strcmp(codeVersion,'y') == true || strcmp(codeVersion,'Y') == true % re run the full fiber photometry analysis
        time_Trim_Start = input('How many seconds of data to be removed from start: '); disp(' ')
        time_Trim_End = input('How many seconds of data to be removed from end: '); disp(' ')
        TDTFiberPhotometry_bilateralGRABNE_Percent(filelocation,rawDataFiles,time_Trim_Start,time_Trim_End);
        
    elseif strcmp(codeVersion,'n') == true || strcmp(codeVersion,'N') == true % load the fiberData and move to next analysis
        time_Trim_Start = input('How many seconds of data to be removed from start: '); disp(' ')        
    
    else
        error('wrong input'); 
        dbquit; % quit the debug mode
    end

%% Block Purpose: [2] Process the Deeplabcut tracked pupil diameter from CSV files
disp('Analyzing Block [2] processing DLC tracked pupil diameter.'); disp(' ')
Pupil_Processing_DLC(animalID,false); % true or false. whether or not to redo the pupil processing

%% BLOCK PURPOSE: [3] Correct the offset between the MScan and LabVIEW acquisiton.
disp('Analyzing Block [3] Correcting LabVIEW time offset.'); disp(' ')
fiberDataFileStruct = dir('*_FiberData.mat');
fiberDataFiles = {fiberDataFileStruct.name}';
fiberDataFileID = char(fiberDataFiles);
trimTime = time_Trim_Start;
% TemplateMatchFiberData_DriftCorrection_DTW(fiberDataFileID,rawDataFileIDs,trimTime);
TemplateMatchFiberData_DriftCorrection_DTW_extreme( ...
    fiberDataFileID, rawDataFileIDs, trimTime, ...
    'useNonlinearDriftFit', true, ...
    'nonlinearStep_sec', 120);

%% BLOCK PURPOSE: [4] Process the RawData structure -> Create Threshold data structure and ProcData structure.
disp('Analyzing Block [4] Creating ProcData files and processing analog data.'); disp(' ')
ProcessRawDataFiles_FP_GRABNE(rawDataFileIDs);

%% The analysis is done
disp('Fiber Photometry Stage Two Processing - Complete.'); disp(' ')
