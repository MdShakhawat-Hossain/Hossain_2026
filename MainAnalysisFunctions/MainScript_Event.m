clear all; clc; close all
mouseIDs = {'NEAChGi001','NEAChGi002'};
% mouseIDs = {'NEACh009','NEACh010','NEACh011'};
% mouseIDs = {'NEAChM002','NEAChM003'};
% mouseIDs = {'NEACh012','NEACh013'};
% mouseIDs = {'NEACh009','NEACh010','NEACh011','NEAChGi001','NEAChGi002','NEAChChR2002'}; 
% mouseIDs = {'ATM02'};
% mouseIDs = {'NEACh060','NEACh061'};
% mouseIDs = {'NEACh056','NEACh059','NEACh037'};
mouseIDs =  {'NEACh007','NEACh008','NEACh009','NEACh010','NEACh011', 'NEAChGi001','NEAChGi002','NEAChChR2002'};

% mouseIDs = {'NEACh060','NEACh061','NEACh065','NEACh066'};

%% Force only Stim + Opto (even if files exist); skip Whisk/Movement:
Analyze_Events(mouseIDs, 'doStim',true,'doOpto',false,'doWhisk',true,'doMovement',true,'forceStim', true,'forceOpto',false,'forceWhisk',true,'forceMove',true);
%%

cfg = struct();
cfg.labels.data.CBVLH = 'CBV LH'; %VCBV LH
cfg.labels.data.CBVRH = 'CBV RH'; %CBV RH
cfg.labels.data.NE    = 'NE'; %NE Mutant
cfg.labels.data.ACh   = 'ACh'; %ACh Mutant
cfg.labels.data.Pupil = 'Pupil (zD)';

cfg.ylims.stim     = [-1 3];
cfg.ylims.whisk    = [-1 3];
cfg.ylims.movement = [-1 3];

cfg.ylims.opto.left      = [-1 0.5];
cfg.ylims.opto.right     = [-1.5 1];

cfg.ylims.optopupil.left  = [-1 0.5];
cfg.ylims.optopupil.right = [-2.5 1.5];

% Stim: Ipsi vs Contra for specific animals
Plot_Events('stim', mouseIDs, 'saveFigs','y', 'cfg', cfg);

% Whisk: all subgroups for these animals
Plot_Events('whisk', mouseIDs, 'saveFigs','y', 'cfg', cfg);

% Movement
Plot_Events('movement', mouseIDs, 'saveFigs','y', 'cfg', cfg);

% Opto
% mouseIDs = {'NEACh056','NEACh059','NEACh065','NEACh066'};
% mouseIDs = {'NEACh067'};
% Plot_Events('opto', mouseIDs, 'saveFigs','y', 'cfg', cfg);
% % 
% Plot_Events('optopupil', mouseIDs, 'saveFigs','y', 'cfg', cfg);

%
% Plot_EvokedResponse_Trials({'NEAChGi002'}, 'redo', true, 'saveFigs','y');