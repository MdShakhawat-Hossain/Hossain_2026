% PURPOSE Local read-only dependency; original copyright and documentation follow.
% SOURCE Pre-Processing Functions\FP Sleep Scoring\ConvertDateTime_IOS.m
function [fileDateTime] = ConvertDateTime_IOS_CaMKIIa(fileInfo)
%________________________________________________________________________________________________________________________
% Written by Kevin L. Turner
% The Pennsylvania State University, Dept. of Biomedical Engineering
% https://github.com/KL-Turner
%
% Adapted from code written by Dr. Aaron T. Winder: https://github.com/awinde
%________________________________________________________________________________________________________________________

year = ['20' fileInfo(1:2)];
dateMonth = ConvertDate_FP_CaMKIIa(fileInfo(1:6));
month = dateMonth(1:3);
date = dateMonth(4:5);
hours = fileInfo(8:9);
minutes = fileInfo(11:12);
seconds = fileInfo(14:15);
fileDateTime = [date '-' month '-' year ' ' hours ':' minutes ':' seconds];

end
