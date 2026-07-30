%% Plot PSD from all FiberData.mat files in folder
clear; clc;

% ---------------- settings ----------------
fileStruct = dir('*_ProcData.mat');
Fs = 30;

params = [];
params.tapers = [9 17];
params.pad = 1;
params.Fs = Fs;
params.fpass = [0 0.5];   % only compute up to 0.5 Hz
params.trialave = 1;

smoothWin = 7;   % increase if still too noisy
useLogY = true;

% ---------------- check files ----------------
if isempty(fileStruct)
    error('No *_ProcData.mat files found in this folder.');
end

% ---------------- figure ----------------
figure('Color','w');
hold on;

legendEntries = {};
allS = [];
f_ref = [];

% ---------------- loop through files ----------------
for ii = 1:length(fileStruct)
    fileName = fileStruct(ii).name;
    S = load(fileName,'ProcData');

    % skip if expected field is missing
    % if ~isfield(S,'ProcData') || ...
    %    ~isfield(S.FiberData,'NE') || ...
    %    ~isfield(S.FiberData.NE,'dFF0_p') || ...
    %    ~isfield(S.FiberData.NE.dFF0_p,'F560')
    %     warning('Skipping %s: missing FiberData.NE.dFF0_p.F560', fileName);
    %     continue;
    % end
    x = S.ProcData.data.GFP.P_ACh;
    x = x(:);   % force column

    % skip bad traces
    if isempty(x) || all(isnan(x))
        warning('Skipping %s: empty or all-NaN trace', fileName);
        continue;
    end

    % remove NaNs if needed
    goodIdx = isfinite(x);
    x = x(goodIdx);

    if numel(x) < Fs*10
        warning('Skipping %s: trace too short', fileName);
        continue;
    end

    % preprocess
    x = detrend(x,'constant');

    % PSD
    [Pxx,f] = mtspectrumc(x,params);

    % smooth PSD a little
    Pxx_smooth = smoothdata(Pxx,'movmean',smoothWin);

    % save for average
    if isempty(f_ref)
        f_ref = f;
        allS = Pxx_smooth(:);
    else
        if numel(f) == numel(f_ref) && all(abs(f - f_ref) < 1e-10)
            allS(:,end+1) = Pxx_smooth(:); %#ok<SAGROW>
        else
            warning('Skipping average add for %s: frequency axis mismatch', fileName);
        end
    end

    % plot individual trace
    plot(f, Pxx_smooth, 'LineWidth', 1);

    % cleaner legend entry
    [~,baseName,~] = fileparts(fileName);
    legendEntries{end+1} = baseName; %#ok<SAGROW>
end

% ---------------- optional mean PSD ----------------
% if ~isempty(allS)
%     meanS = mean(allS,2,'omitnan');
%     plot(f_ref, meanS, 'k', 'LineWidth', 3);
%     legendEntries{end+1} = 'Mean';
% end

% ---------------- formatting ----------------
xlabel('Frequency (Hz)');
ylabel('Power');
title('PSD of CaMKIIa');
xlim([0 0.5]);

if useLogY
    set(gca,'YScale','log');
end

box off;
grid on;

legend(legendEntries, 'Interpreter','none', 'Location','bestoutside');