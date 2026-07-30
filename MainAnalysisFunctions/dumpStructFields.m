function dumpStructFields(S, filename)
% dumpStructFields(S, filename)
% Writes the structure field hierarchy of S to the text file `filename`.
% Only structure fields and substructure names are expanded. Non-struct
% leaves are listed with their class and size (contents are NOT printed).
%
% Example:
%   dumpStructFields(myStruct, 'structure_fields.txt')

    if nargin < 2 || isempty(filename)
        filename = 'struct_fields.txt';
    end

    fid = fopen(filename, 'w');
    if fid == -1
        error('Could not open file "%s" for writing.', filename);
    end

    try
        recurseStruct(S, '', fid);
    catch ME
        fclose(fid);
        rethrow(ME);
    end

    fclose(fid);
end

function recurseStruct(x, path, fid)
    % path is the hierarchical prefix (e.g. 'root.field.subfield')
    if isstruct(x)
        n = numel(x);
        if n > 1
            % struct array: we show indices and recurse into each element
            for i = 1:n
                recurseStruct(x(i), sprintf('%s(%d)', path, i), fid);
            end
            return
        end

        fn = fieldnames(x);
        if isempty(fn)
            fprintf(fid, '%s : <empty struct>\n', blankPrefix(path));
            return
        end

        for k = 1:numel(fn)
            f = fn{k};
            if isempty(path)
                full = f;
            else
                full = sprintf('%s.%s', path, f);
            end

            val = x.(f);
            if isstruct(val)
                % indicate it's a struct, then recurse
                fprintf(fid, '%s : struct\n', full);
                recurseStruct(val, full, fid);
            elseif iscell(val)
                % cell could contain structs -> check
                sIdx = cellfun(@(c) isstruct(c), val);
                if any(sIdx(:))
                    fprintf(fid, '%s : cell containing struct(s)\n', full);
                    % recurse into each cell element that is a struct
                    for ci = 1:numel(val)
                        if isstruct(val{ci})
                            recurseStruct(val{ci}, sprintf('%s{%d}', full, ci), fid);
                        end
                    end
                else
                    % non-struct cell: print short info
                    fprintf(fid, '%s : cell (%s)\n', full, sizeToStr(val));
                end
            else
                % leaf that is not a struct or cell-of-structs — print class+size
                fprintf(fid, '%s : %s\n', full, leafInfo(val));
            end
        end
    else
        % Not a struct at this path; print info
        fprintf(fid, '%s : %s\n', blankPrefix(path), leafInfo(x));
    end
end

function s = leafInfo(v)
    if isempty(v)
        s = '<empty>';
    else
        try
            s = sprintf('%s %s', class(v), sizeToStr(v));
        catch
            s = class(v);
        end
    end
end

function s = sizeToStr(v)
    sz = size(v);
    s = sprintf('[%s]', strjoin(arrayfun(@num2str, sz, 'UniformOutput', false), 'x'));
end

function p = blankPrefix(path)
    if isempty(path)
        p = '<root>';
    else
        p = path;
    end
end
