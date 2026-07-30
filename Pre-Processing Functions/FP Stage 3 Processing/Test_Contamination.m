% ProcData = S.ProcData;
puffTimes = GetPuffTimes_FP(ProcData);
restFlags = ProcData.flags.rest;

% Plot rest epochs vs puff times
figure;
hold on;
for r = 1:length(restFlags.eventTime)
    restStart = restFlags.eventTime(r) - restFlags.duration(r);
    restEnd = restFlags.eventTime(r);
    
    % Plot rest periods (blue)
    plot([restStart, restEnd], [r, r], 'b-', 'LineWidth', 10);
    
    % Check overlap with puffs (red dots)
    nearbyPuffs = puffTimes(abs(puffTimes - (restStart+restEnd)/2) < 2);
    for p = nearbyPuffs
        plot(p, r-0.2, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
    end
end
plot(puffTimes, zeros(size(puffTimes)), 'ro', 'MarkerSize', 6);
xlabel('Time (s)'); ylabel('Rest Epoch #'); title('Rest Periods vs Puff Times');


function [puffTimes] = GetPuffTimes_FP(ProcData)
%________________________________________________________________________________________________________________________
% Purpose: Retrieves all stimulation times from ProcData.data.stimulations.
% Inputs:
%   ProcData - Structure containing trial data
% Outputs:
%   puffTimes - Vector of all stimulation times
%________________________________________________________________________________________________________________________

try
    solNames = fieldnames(ProcData.data.stimulations);
catch
    solNames = fieldnames(ProcData.data.solenoids);
end
puffList = cell(1, length(solNames));
for sN = 1:length(solNames)
    try
        puffList{sN} = ProcData.data.stimulations.(solNames{sN});
    catch
        puffList{sN} = ProcData.data.solenoids.(solNames{sN});
    end
end
puffTimes = cell2mat(puffList);

end