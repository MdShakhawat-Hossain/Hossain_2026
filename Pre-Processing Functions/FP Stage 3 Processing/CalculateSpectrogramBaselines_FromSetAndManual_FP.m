function RestingBaselines = CalculateSpectrogramBaselines_FromSetAndManual_FP( ...
    animal, neuralDataTypes, trialDuration_sec, RestingBaselines, ManualBaselineFileList, varargin)

assert(isfield(RestingBaselines,'setDuration') && isfield(RestingBaselines.setDuration,'baselineFileInfo'), ...
    'RestingBaselines.setDuration.baselineFileInfo is required.');
assert(isfield(ManualBaselineFileList,'manualSelection') && ...
       isfield(ManualBaselineFileList.manualSelection,'global'), ...
       'ManualBaselineFileList.manualSelection.global is required.');

% ---------------- NEW: whichSpec option (default = 'AB') ----------------
p = inputParser;
p.addParameter('whichSpec','AB',@(x) (ischar(x) || isstring(x) || iscellstr(x)));
p.parse(varargin{:});
whichSpec = p.Results.whichSpec;

doA = false; doB = false;
if iscell(whichSpec)
    whichSpec = upper(string(whichSpec));
    doA = any(whichSpec == "A");
    doB = any(whichSpec == "B");
else
    whichSpec = upper(string(whichSpec));
    doA = contains(whichSpec,"A");
    doB = contains(whichSpec,"B");
end
% ----------------------------------------------------------------------

winMap = getManualWindowsMap(ManualBaselineFileList.manualSelection.global);  % now normalized MonDD keys

for a = 1:numel(neuralDataTypes)
    neuralDataType = neuralDataTypes{a};
    bfNode = RestingBaselines.setDuration.baselineFileInfo.(neuralDataType);
    leafPaths = findLeavesWithTriplet(bfNode);

    dayAcc_oneB = struct();
    dayAcc_fiveA= struct();

    for lp = 1:numel(leafPaths)
        path = leafPaths{lp};
        leaf = getLeaf(bfNode, path);

        fileIDs   = toCellStr(leaf.fileIDs);
        durations = leaf.durations(:);
        evTimes   = leaf.eventTimes(:);
        assert(numel(fileIDs)==numel(durations) && numel(fileIDs)==numel(evTimes), ...
            'Size mismatch among fileIDs/durations/eventTimes at leaf %s', strjoin(path,'.'));

        uFiles = unique(fileIDs,'stable');

        for f = 1:numel(uFiles)
            fileID = uFiles{f};
            % derive normalized MonDD from first 6 chars of fileID
            dayKey6 = fileID(1:6);
            MonDD   = normalizeDayKey(dayKey6);   % <-- normalize here

            assert(isfield(winMap, MonDD), 'No manual windows for day %s', MonDD);
            m = winMap.(MonDD);
            assert(isKey(m, fileID), 'No manual windows for fileID %s (day %s)', fileID, MonDD);
            W = m(fileID);

            % ---------------- Load spectrograms (guarded) ----------------
            if doA
                Sa = load([animal '_' fileID '_SpecDataA.mat'],'SpecData');
                S5A = Sa.SpecData.(neuralDataType).S;
                T5A = round(Sa.SpecData.(neuralDataType).T,3);
                binSize5A = 5;
            end
            if doB
                Sb = load([animal '_' fileID '_SpecDataB.mat'],'SpecData');
                S1B = Sb.SpecData.(neuralDataType).S;
                T1B = round(Sb.SpecData.(neuralDataType).T,1);
                binSize1B = 10;
            end
            % -------------------------------------------------------------

            idxFile = strcmp(fileIDs, fileID);
            evT  = evTimes(idxFile);
            evD  = durations(idxFile);

            segs1B = [];
            segs5A = [];

            for i = 1:numel(evT)
                t0 = round(evT(i),1);
                d  = round(evD(i),1);
                t1 = t0 + d;

                inside = any( (t0 >= W(:,1)) & (t1 <= W(:,2)) );
                if ~inside, continue; end

                % ---------------- B segments (guarded) ----------------
                if doB
                    if t0 >= 0.5 && (t1) <= (trialDuration_sec - 0.5)
                        [~,startIdx1B] = min(abs(T1B - t0));
                        durCols1B = d*binSize1B - 1;
                        cols1B = startIdx1B:(startIdx1B + durCols1B);
                        segs1B = [segs1B, S1B(:, cols1B)]; %#ok<AGROW>
                    end
                end

                % ---------------- A segments (guarded) ----------------
                if doA
                    if t0 >= 5 && (t1) <= (trialDuration_sec - 5)
                        [~,startIdx5A] = min(abs(T5A - t0));
                        durCols5A = floor(d*binSize5A) - 1;
                        cols5A = startIdx5A:(startIdx5A + durCols5A);
                        segs5A = [segs5A, S5A(:, cols5A)]; %#ok<AGROW>
                    end
                end
            end

            if doB && ~isempty(segs1B)
                S_avg1B = mean(segs1B, 2);
                if ~isfield(dayAcc_oneB, MonDD)
                    dayAcc_oneB.(MonDD) = S_avg1B;
                else
                    dayAcc_oneB.(MonDD) = [dayAcc_oneB.(MonDD), S_avg1B]; %#ok<AGROW>
                end
            end
            if doA && ~isempty(segs5A)
                S_avg5A = mean(segs5A, 2);
                if ~isfield(dayAcc_fiveA, MonDD)
                    dayAcc_fiveA.(MonDD) = S_avg5A;
                else
                    dayAcc_fiveA.(MonDD) = [dayAcc_fiveA.(MonDD), S_avg5A]; %#ok<AGROW>
                end
            end
        end
    end

    % finalize per-day means
    MonDDs = unique([fieldnames(dayAcc_oneB); fieldnames(dayAcc_fiveA)]);
    for d = 1:numel(MonDDs)
        day = MonDDs{d};
        if doB && isfield(dayAcc_oneB, day)
            RestingBaselines.Spectrograms.(neuralDataType).oneSecB.(day) = mean(dayAcc_oneB.(day), 2);
        end
        if doA && isfield(dayAcc_fiveA, day)
            RestingBaselines.Spectrograms.(neuralDataType).fiveSecA.(day) = mean(dayAcc_fiveA.(day), 2);
        end
    end
end
end

% --- helpers (unchanged except added normalizeDayKey) ---
function paths = findLeavesWithTriplet(S)
paths = {};
if ~isstruct(S), return; end
fn = fieldnames(S);
if all(isfield(S, {'fileIDs','durations','eventTimes'}))
    paths{end+1} = {};
end
for k = 1:numel(fn)
    f = fn{k};
    if isstruct(S.(f))
        sub = findLeavesWithTriplet(S.(f));
        for i = 1:numel(sub)
            paths{end+1} = [{f}, sub{i}]; %#ok<AGROW>
        end
    end
end
end

function leaf = getLeaf(node, path)
if isempty(path), leaf = node; else, leaf = getfield(node, path{:}); end
end

function C = toCellStr(x)
if iscell(x)
    C = x(:);
elseif ischar(x)
    C = cellstr(x);
else
    error('fileIDs must be cellstr or char.');
end
end

function MonDD = normalizeDayKey(k)
% Accept either 'yyMMdd' (e.g., '240618') or already 'MonDD' (e.g., 'Jun18')
k = char(k);
if numel(k) >= 6 && all(isstrprop(k(1:6),'digit'))
    mm = str2double(k(3:4));
    dd = str2double(k(5:6));
    months = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
    if mm>=1 && mm<=12
        MonDD = sprintf('%s%02d', months{mm}, dd);
        return
    end
end
% otherwise assume it's already MonDD-like
MonDD = k;
end

function winMap = getManualWindowsMap(MTglobal)
% Build winMap.(MonDD) = containers.Map(fileID -> [nWin x 2])
% Normalizes any day key (e.g., '240618' or 'Jun18') to 'MonDD' style.

days_raw = fieldnames(MTglobal);
winMap = struct();

for d = 1:numel(days_raw)
    dayKeyIn = days_raw{d};
    MonDD = normalizeDayKey(dayKeyIn);   % <-- normalize here

    node = MTglobal.(dayKeyIn);
    % Expect exact fields; no fail-safes:
    fids = node.fileIDs;
    W    = node.timeWindows;

    if ischar(fids), fids = cellstr(fids); end
    assert(iscell(fids) && isnumeric(W) && size(W,2)==2 && numel(fids)==size(W,1), ...
        'manualSelection.global.%s must have matching fileIDs/timeWindows', dayKeyIn);

    m = containers.Map('KeyType','char','ValueType','any');
    for i = 1:numel(fids)
        fid = strtrim(fids{i});
        if isKey(m, fid)
            m(fid) = [m(fid); W(i,:)];
        else
            m(fid) = W(i,:);
        end
    end
    winMap.(MonDD) = m;   % store under normalized day
end
end
