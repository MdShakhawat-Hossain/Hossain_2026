% PURPOSE Local read-only dependency; original copyright and documentation follow.
% SOURCE Pre-Processing Functions\FP Stage 3 Processing\FilterEvents_IOS.m
function FiltArray = FilterEvents_IOS_CaMKIIa(DataStruct, Criteria)
%__________________________________________________________________________
% FilterEvents_IOS_CaMKIIa  (robust)
% Filters an event structure according to user-defined criteria.
%
% Supports comparisons:
%   'gt'    : greater than
%   'lt'    : less than
%   'equal' : equality (works for numeric/logical, char, string, cellstr)
%
% Robustness features:
%   - Aligns criterion outputs to n = size(DataStruct.data,1)
%   - Accepts row/col vectors; reshapes to n×1
%   - For per-sample vectors of length t = size(DataStruct.data,2),
%       reduces with all(...) to a scalar decision and replicates to n×1
%   - For cell arrays: computes one boolean per event (min(n,numel(field)))
%   - String/char equality handled case-insensitively
%   - If a field truly mismatches, warns and skips that criterion
%__________________________________________________________________________

% ----- Validate criteria lists -----
FName = Criteria.Fieldname;
Comp  = Criteria.Comparison;
Val   = Criteria.Value;
if numel(FName) ~= numel(Comp) || numel(FName) ~= numel(Val)
    error('FilterEvents_IOS_CaMKIIa:BadCriteria', ...
        'Fieldname/Comparison/Value must be the same length.');
end

% ----- Determine event and sample counts -----
if ~isfield(DataStruct,'data')
    error('FilterEvents_IOS_CaMKIIa:NoData','DataStruct.data is missing.');
end
n = size(DataStruct.data, 1);   % number of events (rows)
t = size(DataStruct.data, 2);   % samples per event (columns)

FiltArray = true(n,1);          % start with all events included

% ----- Apply each criterion and AND them together -----
for k = 1:numel(FName)
    fld = FName{k};
    if ~isfield(DataStruct, fld)
        error('FilterEvents_IOS_CaMKIIa:MissingField','Criteria field "%s" not found.', fld);
    end
    comp = Comp{k};
    val  = Val{k};
    fieldVal = DataStruct.(fld);

    try
        IndFilt = buildIndFilt(fieldVal, comp, val, n, t, fld);
        % ensure column logical of length n
        IndFilt = logical(IndFilt(:));
        if numel(IndFilt) ~= n
            error('FilterEvents_IOS_CaMKIIa:InternalShape','IndFilt must be %d×1, got %d.', n, numel(IndFilt));
        end
    catch ME
        % Skip this criterion but keep others
        warning('FilterEvents_IOS_CaMKIIa:CriterionError', ...
            'Problem applying criterion on field "%s": %s. Skipping this criterion.', ...
            fld, ME.message);
        IndFilt = true(n,1);
    end

    FiltArray = FiltArray & IndFilt;
end
end

% ========================= helper functions ==============================

function IndFilt = buildIndFilt(fieldVal, comp, val, n, t, fldname)
% Build an n×1 logical filter for one criterion/field.

switch comp
    case 'gt'
        IndFilt = applyNumericComp(fieldVal, @gt, val, n, t, fldname);

    case 'lt'
        IndFilt = applyNumericComp(fieldVal, @lt, val, n, t, fldname);

    case 'equal'
        IndFilt = applyEqualComp(fieldVal, val, n, t, fldname);

    otherwise
        error('FilterEvents_IOS_CaMKIIa:BadComparison','Unsupported comparison "%s".', comp);
end
end

function IndFilt = applyNumericComp(fieldVal, opFcn, val, n, t, fldname)
% Handles 'gt' or 'lt' for numeric/logical content; cell arrays allowed.

if iscell(fieldVal)
    % Per-event cell array -> reduce each to one boolean via all(op)
    IndFilt = false(n,1);
    m = min(n, numel(fieldVal));
    for i = 1:m
        v = fieldVal{i};
        if ischar(v) || isstring(v)
            error('Field "%s" is cell of char/string; cannot use numeric comparison.', fldname);
        end
        IndFilt(i) = all(opFcn(v, val));
    end
    if m < n
        % remaining (if any) default to false (conservative)
        IndFilt(m+1:n) = false;
    end

else
    fv = fieldVal;
    if isvector(fv)
        fv = fv(:);
        if numel(fv) == n
            % per-event numeric vector
            IndFilt = opFcn(fv, val);

        elseif numel(fv) == t
            % per-sample vector shared across events -> reduce to scalar
            ok = all(opFcn(fv, val));
            IndFilt = repmat(ok, n, 1);

        else
            warning('FilterEvents_IOS_CaMKIIa:LenMismatch', ...
                'Field "%s" length (%d) != events (%d) or samples (%d). Skipping.', ...
                fldname, numel(fv), n, t);
            IndFilt = true(n,1);
        end

    else
        % Matrix: prefer per-event rows
        sz = size(fv);
        if sz(1) == n
            IndFilt = all(opFcn(fv, val), 2);
        elseif sz(2) == n
            IndFilt = all(opFcn(fv, val), 1).';
        else
            warning('FilterEvents_IOS_CaMKIIa:ShapeMismatch', ...
                'Field "%s" is matrix %s not per-event. Skipping.', ...
                fldname, mat2str(sz));
            IndFilt = true(n,1);
        end
    end
end
end

function IndFilt = applyEqualComp(fieldVal, val, n, t, fldname)
% Equality for numeric/logical/char/string/cellstr.

% Normalize comparison target to string or numeric as appropriate
if ischar(val) || isstring(val) || (iscell(val) && ischar(val{1}))
    targetStr = string(val); targetStr = targetStr(1);
    isStringCompare = true;
else
    isStringCompare = false;
end

if iscell(fieldVal)
    % Cell per event: support cellstr, mixed strings/chars, or numeric cells
    IndFilt = false(n,1);
    m = min(n, numel(fieldVal));
    for i = 1:m
        v = fieldVal{i};
        if isStringCompare
            IndFilt(i) = strcmpi(string(v), targetStr);
        else
            IndFilt(i) = isequal(v, val) || (isnumeric(v) && isequal(v, val));
        end
    end
    if m < n
        IndFilt(m+1:n) = false;
    end

elseif isstring(fieldVal) || ischar(fieldVal)
    fv = string(fieldVal);
    if isscalar(fv)
        % One label for all events
        if ~isStringCompare
            error('Field "%s" is string/char but comparison value is not string/char.', fldname);
        end
        ok = strcmpi(fv, targetStr);
        IndFilt = repmat(ok, n, 1);
    else
        fv = fv(:);
        if numel(fv) ~= n
            warning('FilterEvents_IOS_CaMKIIa:LenMismatch', ...
                'Field "%s" length (%d) != events (%d). Skipping.', fldname, numel(fv), n);
            IndFilt = true(n,1);
        else
            if ~isStringCompare
                error('Field "%s" is string array but comparison value is not string/char.', fldname);
            end
            IndFilt = strcmpi(fv, targetStr);
        end
    end

else
    % Numeric/logical equality
    fv = fieldVal;
    if isvector(fv)
        fv = fv(:);
        if numel(fv) == n
            IndFilt = (fv == val);
        elseif numel(fv) == t
            ok = all(fv == val);
            IndFilt = repmat(ok, n, 1);
        else
            warning('FilterEvents_IOS_CaMKIIa:LenMismatch', ...
                'Field "%s" length (%d) != events (%d) or samples (%d). Skipping.', ...
                fldname, numel(fv), n, t);
            IndFilt = true(n,1);
        end
    else
        sz = size(fv);
        if sz(1) == n
            IndFilt = all(fv == val, 2);
        elseif sz(2) == n
            IndFilt = all(fv == val, 1).';
        else
            warning('FilterEvents_IOS_CaMKIIa:ShapeMismatch', ...
                'Field "%s" is matrix %s not per-event. Skipping.', ...
                fldname, mat2str(sz));
            IndFilt = true(n,1);
        end
    end
end
end
