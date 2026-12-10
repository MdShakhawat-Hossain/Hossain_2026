% PURPOSE Local read-only dependency; original copyright and documentation follow.
% SOURCE Pre-Processing Functions\FP Stage 2 Processing\ConvertDate_FP.m
function out = ConvertDate_FP_CaMKIIa(dateTag)
% Convert various date tokens to 'mmmdd' (e.g., 'Mar26').
% Accepts: '250326' (YYMMDD), '20250326', '2025-03-26', '26-Mar-2025',
%          datenum, datetime, char, string. Returns '' if unknown.

    % Vectorized handling
    if iscell(dateTag)
        out = cellfun(@ConvertDate_FP_CaMKIIa, dateTag, 'UniformOutput', false);
        return
    end

    % Normalize input
    if isa(dateTag,'datetime')
        dt = dateTag;
    elseif isnumeric(dateTag) && isscalar(dateTag)
        % Assume MATLAB serial date number
        dt = datetime(dateTag,'ConvertFrom','datenum','Format','MMMdd');
    elseif isstring(dateTag) || ischar(dateTag)
        tok = strtrim(char(dateTag));

        % Already like 'Mar26'?
        if ~isempty(regexp(tok, '^[A-Za-z]{3}\d{1,2}$', 'once'))
            out = tok; return
        end

        % Try common explicit formats first
        tryOrder = { ...
            'yyyyMMdd', 'yyyy-MM-dd', 'dd-MMM-yyyy', 'MM/dd/yyyy', ...
            'dd/MM/yyyy', 'dd.MM.yyyy', 'MMM dd, yyyy', 'dd MMM yyyy' ...
        };
        dt = NaT;
        for k = 1:numel(tryOrder)
            try
                dt = datetime(tok,'InputFormat',tryOrder{k});
                break
            catch
            end
        end

        % Fallback: 6-digit compact token (YYMMDD or YYYYMMDD)
        if isnat(dt)
            dig = regexprep(tok,'\D','');  % keep digits only
            if numel(dig) == 8
                % YYYYMMDD
                Y = str2double(dig(1:4)); M = str2double(dig(5:6)); D = str2double(dig(7:8));
                dt = local_safe_datetime(Y,M,D);
            elseif numel(dig) == 6
                % YYMMDD (assume 2000+YY)
                Y = 2000 + str2double(dig(1:2)); M = str2double(dig(3:4)); D = str2double(dig(5:6));
                % If month invalid but day<=12, try swapped MM<->DD
                if ~(M>=1 && M<=12) && (D>=1 && D<=12)
                    [M,D] = deal(D,M);
                end
                dt = local_safe_datetime(Y,M,D);
            end
        end
    else
        dt = NaT;
    end

    % Finalize
    if ~isnat(dt)
        out = datestr(dt,'mmmdd');  % e.g., 'Mar26'
    else
        out = '';                   % unknown/invalid token
    end
end

function dt = local_safe_datetime(Y,M,D)
% Construct datetime with basic bounds checks; NaT if impossible.
    if ~isfinite(Y) || ~isfinite(M) || ~isfinite(D) || Y<1900 || Y>2100
        dt = NaT; return
    end
    if M<1 || M>12, dt = NaT; return, end
    % Clamp day to month length (prevents indexing errors)
    try
        eom = eomday(Y,M);
        if D<1 || D>eom, dt = NaT; return, end
        dt = datetime(Y,M,D);
    catch
        dt = NaT;
    end
end
