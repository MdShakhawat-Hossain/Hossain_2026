clc;
clear;
close all;

fs = 30;
time_segment = ((13*fs)+1):(26*fs);

load('stim_PopulationMeanCI_All.mat','PopEventStats');

panel = PopEventStats.panels.Contra;

%% CaMK
CaMK_full = panel.GFP_NE.mean(:);

%% CBV from CaMKIIa mice
CBV_raw = panel.CBV_NE.rawUsed;

CBV_full = mean(CBV_raw,1,'omitnan')';

%% CBV 95% CI
N = sum(~isnan(CBV_raw),1);
SEM = std(CBV_raw,0,1,'omitnan') ./ sqrt(N);

tcrit = tinv(0.975,N-1);
tcrit(N < 2) = NaN;

CBV_CI95_full = (tcrit .* SEM)';

%% Select segment
modelData.train_CaMk = CaMK_full(time_segment);
modelData.train_CBV = CBV_full(time_segment);
modelData.train_CBV_CI95 = CBV_CI95_full(time_segment);
modelData.fs = fs;

save('modelData_CaMKIIaOnly.mat','modelData');

fprintf('Saved modelData_CaMKIIaOnly.mat\n');