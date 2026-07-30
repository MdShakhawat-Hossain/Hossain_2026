clc; clear all; close all;

experiments = {};
Plot_Events_CompareGroups('stim', {'Water','Prazosin'}, 'saveFigs','y');


Plot_Events_CompareGroups('whisk', {'Water','Prazosin'}, 'saveFigs','y');
Plot_Events_CompareGroups('opto', {'Water','Prazosin'}, ...
    'saveFigs','y', 'ylimLeft',[-1 0.5], 'ylimRight',[-1.5 1]);

Plot_SleepTransitions_CompareGroups({'Water','Prazosin'}, 'saveFigs','y');

Plot_Events_CompareGroups_MultiExperiment('stim', {'Saline','Atipamezole','Trazodone'}, 'saveFigs','y');
Plot_Events_CompareGroups_MultiExperiment('whisk', {'Saline','Atipamezole','Trazodone'}, 'saveFigs','y');

Plot_SleepTransitions_CompareGroups_MultiExperiment({'Saline','Atipamezole','Trazodone'}, 'saveFigs','y');
