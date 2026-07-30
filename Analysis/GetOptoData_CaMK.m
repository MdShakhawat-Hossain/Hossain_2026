clc; clear; close all;

%% -------------------- SETTINGS --------------------
CaMK_mice   = {'NEACh056','NEACh059','NEACh065','NEACh066'};
cats        = {'PreActive','PreInactive','Caused','NoChange'};   % will auto-skip missing ones
sig_CaMK    = 'P_NE_GFP';
sig_CBV     = 'P_NE_CBV';
sig_Pupil   = 'Pupil';
Fs_assumed  = 30;                                % used only if we must infer time
load('AnalysisResults_CaMKIIa.mat');                     % expects AnalysisResults

%% -------------------- FIND A COMMON tRef --------------------
% Try, in order:
% 1) Any Stim.Time
% 2) Any category timeVector/Time
% 3) Infer from first available Mean length (assume Fs and ±duration/2)
tRef = [];
% pass 1
for i = 1:numel(CaMK_mice)
    m = CaMK_mice{i};
    if ~isfield(AnalysisResults,m) || ~isfield(AnalysisResults.(m),'OptoStim'), continue; end
    OS = AnalysisResults.(m).OptoStim;
    Stim = getStimNode(OS);
    if isfield(Stim,'Time') && ~isempty(Stim.Time)
        tRef = Stim.Time(:)'; break;
    end
end
% pass 2
if isempty(tRef)
    for i = 1:numel(CaMK_mice)
        m = CaMK_mice{i};
        if ~isfield(AnalysisResults,m) || ~isfield(AnalysisResults.(m),'OptoStim'), continue; end
        OS = AnalysisResults.(m).OptoStim;
        Stim = getStimNode(OS);
        for ci = 1:numel(cats)
            cname = cats{ci};
            if ~isfield(Stim,cname), continue; end
            C = Stim.(cname);
            if isfield(C,'timeVector') && ~isempty(C.timeVector)
                tRef = C.timeVector(:)'; break;
            elseif isfield(C,'Time') && ~isempty(C.Time)
                tRef = C.Time(:)'; break;
            end
        end
        if ~isempty(tRef), break; end
    end
end
% pass 3
if isempty(tRef)
    for i = 1:numel(CaMK_mice)
        m = CaMK_mice{i};
        if ~isfield(AnalysisResults,m) || ~isfield(AnalysisResults.(m),'OptoStim'), continue; end
        OS = AnalysisResults.(m).OptoStim;
        Stim = getStimNode(OS);
        for ci = 1:numel(cats)
            cname = cats{ci};
            if ~isfield(Stim,cname), continue; end
            C = Stim.(cname);
            v = firstAvailableMean(C, {sig_CBV, sig_CaMK, sig_Pupil});
            if ~isempty(v)
                N   = numel(v);
                dur = (N-1)/Fs_assumed;
                tRef = linspace(-dur/2, +dur/2, N);
                break;
            end
        end
        if ~isempty(tRef), break; end
    end
end
if isempty(tRef)
    error('Could not determine a time vector. Check OptoStim structure.');
end
T = numel(tRef); M = numel(CaMK_mice);

%% -------------------- PREALLOCATE --------------------
optoData_camk = struct();
for ci = 1:numel(cats)
    cname = cats{ci};
    optoData_camk.(cname).CaMK  = nan(T,M);
    optoData_camk.(cname).CBV   = nan(T,M);
    optoData_camk.(cname).Pupil = nan(T,M);
end

%% -------------------- FILL PER-MOUSE --------------------
for mi = 1:M
    m = CaMK_mice{mi};
    if ~isfield(AnalysisResults,m) || ~isfield(AnalysisResults.(m),'OptoStim'), continue; end
    OS   = AnalysisResults.(m).OptoStim;
    Stim = getStimNode(OS);

    % a mouse-level default time (if present)
    if isfield(Stim,'Time') && ~isempty(Stim.Time)
        tMouse_default = Stim.Time(:)';
    else
        tMouse_default = [];
    end

    for ci = 1:numel(cats)
        cname = cats{ci};
        if ~isfield(Stim,cname), continue; end
        C = Stim.(cname);

        % pick best time vector for THIS category
        if isfield(C,'timeVector') && ~isempty(C.timeVector)
            tMouse = C.timeVector(:)';
        elseif isfield(C,'Time') && ~isempty(C.Time)
            tMouse = C.Time(:)';
        else
            tMouse = tMouse_default;
        end

        % ---- CaMK
        if hasMean(C, sig_CaMK)
            v = C.(sig_CaMK).Mean(:)';
            optoData_camk.(cname).CaMK(:,mi) = alignToRef(v, tMouse, tRef);
        end

        % ---- CBV
        if hasMean(C, sig_CBV)
            v = C.(sig_CBV).Mean(:)';
            optoData_camk.(cname).CBV(:,mi) = alignToRef(v, tMouse, tRef);
        end

        % ---- Pupil
        if hasMean(C, sig_Pupil)
            v = C.(sig_Pupil).Mean(:)';
            optoData_camk.(cname).Pupil(:,mi) = alignToRef(v, tMouse, tRef);
        end
    end
end

%% -------------------- MEANS + 95% CI --------------------
alpha = 0.05;
for ci = 1:numel(cats)
    cname = cats{ci};
    if ~isfield(optoData_camk, cname), continue; end

    % Means
    optoData_camk.(cname).CaMK_mean  = mean(optoData_camk.(cname).CaMK,  2, 'omitnan');
    optoData_camk.(cname).CBV_mean   = mean(optoData_camk.(cname).CBV,   2, 'omitnan');
    optoData_camk.(cname).Pupil_mean = mean(optoData_camk.(cname).Pupil, 2, 'omitnan');

    % CBV CI (per time point)
    X = optoData_camk.(cname).CBV;          % [T x M]
    n = sum(~isnan(X), 2);
    sd  = std(X, 0, 2, 'omitnan');
    sem = sd ./ sqrt(max(n,1));
    tcrit = tinv(1 - alpha/2, max(n-1,1));
    tcrit(n < 2) = NaN;                      % need ≥2 to form CI
    optoData_camk.(cname).CBV_CI95 = tcrit .* sem;

    % quick summary
    fprintf('%-12s  N(CaMK)=%d  N(CBV)=%d  N(Pupil)=%d\n', cname, ...
        sum(~all(isnan(optoData_camk.(cname).CaMK),1)), ...
        sum(~all(isnan(optoData_camk.(cname).CBV),1)), ...
        sum(~all(isnan(optoData_camk.(cname).Pupil),1)));
end

optoData_camk.t    = tRef;
optoData_camk.mice = CaMK_mice(:);
save('optoData_camk.mat','optoData_camk');
disp('Saved optoData_camk.mat');

%% ======================= HELPERS =======================
function Stim = getStimNode(OS)
    % Returns OS.Stim if it exists (some datasets), otherwise OS (categories live directly under OptoStim)
    if  ~isempty(OS)
        Stim = OS.Stim;
    else
        Stim = OS;
    end
end

function tf = hasMean(C, fieldName)
    tf = isfield(C, fieldName) && isfield(C.(fieldName), 'Mean') && ~isempty(C.(fieldName).Mean);
end

function vref = alignToRef(v, tMouse, tRef)
    % If lengths match, use directly. Otherwise, interpolate.
    v = v(:)'; T = numel(tRef);
    if numel(v) == T
        vref = v(:);
        return;
    end
    if ~isempty(tMouse) && numel(tMouse) == numel(v)
        vref = interp1(tMouse, v, tRef, 'linear', 'extrap')';
    else
        % fall back: assume v spans the same time range as tRef
        tloc = linspace(tRef(1), tRef(end), numel(v));
        vref = interp1(tloc, v, tRef, 'linear', 'extrap')';
    end
end

function v = firstAvailableMean(C, fieldsInOrder)
    v = [];
    for k = 1:numel(fieldsInOrder)
        f = fieldsInOrder{k};
        if isfield(C,f) && isfield(C.(f),'Mean') && ~isempty(C.(f).Mean)
            v = C.(f).Mean;
            return;
        end
    end
end
