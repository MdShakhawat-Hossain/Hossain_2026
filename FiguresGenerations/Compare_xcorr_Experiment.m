clc; clear; close all

rootFolder = {'N:\ShakDrive_10A\NEACh'};
saline_animalIDs = {'NEACh009', 'NEACh010','NEACh011'};

atip_animalIDs = {'NEACh009', 'NEACh010','NEACh011'};

traz_animalIDs = {'NEACh009', 'NEACh010','NEACh011'};

PlotCrossCorrelation_Population_MultiExp(rootFolder, true, ...
    {'Atipamezole','Trazodone','Saline'}, ...
    {saline_animalIDs, atip_animalIDs, traz_animalIDs});


%% 2-experiment example (Water vs Prazosin) — works the same
clc; clear; close all

rootFolder = {'H:\CaMKIIa_Pharmacology'};
water_animalIDs = {'NEACh056', 'NEACh059','NEACh065','NEACh066'};

prazosin_animalIDs = {'NEACh056', 'NEACh059','NEACh065','NEACh066'};

PlotCrossCorrelation_Population_MultiExp(rootFolder, true, ...
    {'Prazosin','Water'}, ...
    {water_animalIDs, prazosin_animalIDs});


