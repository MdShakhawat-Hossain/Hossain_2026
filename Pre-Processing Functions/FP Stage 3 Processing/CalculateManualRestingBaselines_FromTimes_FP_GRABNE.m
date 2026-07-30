function RB = CalculateManualRestingBaselines_FromTimes_FP_GRABNE(ManualTimes, dataTypes)
% Build baselines from manual windows.
% Stores mean/std at:
%   RB.manualSelection.<dataType>.<MonDD>.mean / .std
% Or, when true subtypes exist:
%   RB.manualSelection.<dataType>.<subType>.<MonDD>.mean / .std

RB = struct();

% ---------- unwrap "global" if that's where the days live ----------
if isstruct(ManualTimes) && isfield(ManualTimes,'global') ...
        && isstruct(ManualTimes.global) && ~isempty(fieldnames(ManualTimes.global))
    MT = ManualTimes.global;
else
    MT = ManualTimes;
end

if nargin < 2 || isempty(dataTypes)
    dataTypes = fieldnames(MT);
end

dayKeys = fieldnames(MT);
for d = 1:numel(dayKeys)
    dayKey = dayKeys{d};
    % some files already store MonDD like 'Jun18'; keep as-is
    monDD  = dayKey_to_MonDD(dayKey);

    % datatypes present under this day
    typesHere = fieldnames(MT.(dayKey));
    for t = 1:numel(typesHere)
        dt = typesHere{t};
        if ~isstruct(MT.(dayKey).(dt)), continue; end

        node = MT.(dayKey).(dt);

        % ------- CASE A: samples directly under datatype ------
        if isfield(node,'samples')
            evMeans = cellfun(@(x) mean(x), force_cell_of_vectors(node.samples));
            mu = mean(evMeans);  sg = std(evMeans,0);
            RB = set_in_struct(RB, {'manualSelection', dt, monDD, 'mean'}, mu);
            RB = set_in_struct(RB, {'manualSelection', dt, monDD, 'std'},  sg);
            continue
        end

        % ------- CASE B: samples under subtypes ---------------
        subs = fieldnames(node);
        for s = 1:numel(subs)
            sub = subs{s};
            if ~isstruct(node.(sub)) || ~isfield(node.(sub),'samples')
                continue
            end

            evMeans = cellfun(@(x) mean(x), force_cell_of_vectors(node.(sub).samples));
            mu = mean(evMeans);  sg = std(evMeans,0);

            % drop the 'direct' layer if present
            if strcmpi(sub,'direct')
                basePath = {'manualSelection', dt, monDD};
            else
                basePath = {'manualSelection', dt, sub, monDD};
            end
            RB = set_in_struct(RB, [basePath, {'mean'}], mu);
            RB = set_in_struct(RB, [basePath, {'std'}],  sg);
        end
    end
end
end

% ----------------- helpers -----------------
function monDD = dayKey_to_MonDD(dayKey)
% If already like 'Jun18', return as-is. If 'yyyymmdd' or 'mmdd',
% try to convert to MonDD. Otherwise, pass through.
if ~ischar(dayKey) || numel(dayKey) < 4
    monDD = char(dayKey); return
end
% try yyyymmdd
if numel(dayKey) >= 8 && all(isstrprop(dayKey,'digit'))
    mm = str2double(dayKey(5:6)); dd = str2double(dayKey(7:8));
elseif numel(dayKey) >= 4 && all(isstrprop(dayKey,'digit'))
    mm = str2double(dayKey(1:2)); dd = str2double(dayKey(3:4));
else
    monDD = dayKey; return
end
months = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
if mm>=1 && mm<=12 && dd>=1 && dd<=31
    monDD = sprintf('%s%02d', months{mm}, dd);
else
    monDD = dayKey;
end
end

function S = set_in_struct(S, path, value)
if isempty(path), S = value; return; end
head = path{1};
if numel(path) == 1
    S.(head) = value;
else
    if ~isfield(S, head) || ~isstruct(S.(head)), S.(head) = struct(); end
    S.(head) = set_in_struct(S.(head), path(2:end), value);
end
end

function C = force_cell_of_vectors(x)
if iscell(x)
    C = x(:);
else
    if isvector(x)
        C = {x(:)};
    else
        % treat rows as separate event windows
        C = arrayfun(@(r) x(r,:), (1:size(x,1))', 'UniformOutput', false);
    end
end
end
