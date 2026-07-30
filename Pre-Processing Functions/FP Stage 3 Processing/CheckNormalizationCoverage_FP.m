function CheckNormalizationCoverage_FP(DataStruct)
%________________________________________________________________________________________________________________________
%
% Purpose:
%   Verify that normalization was applied consistently across all fields
%   of a GRABNE-style DataStruct.
%
%   Scans every dataType, subDataType, and behavioral field.
%   Reports missing or mismatched NormData fields, and overall coverage.
%
% Usage:
%   CheckNormalizationCoverage_FP(EventData) 
%   CheckNormalizationCoverage_FP(RestData)
%________________________________________________________________________________________________________________________

fprintf('\n=============================================================\n');
fprintf('  Checking normalization coverage for DataStruct\n');
fprintf('=============================================================\n');

dataTypes = fieldnames(DataStruct);

% Counters
totalNodes = 0;
normNodes  = 0;
missingNodes = {};

for d = 1:numel(dataTypes)
    dataType = dataTypes{d};
    subFields = fieldnames(DataStruct.(dataType));

    for s = 1:numel(subFields)
        subName = subFields{s};
        subNode = DataStruct.(dataType).(subName);

        % Gather candidate behavioral subfields
        if isstruct(subNode)
            allFields = fieldnames(subNode);
            for f = 1:numel(allFields)
                fld = allFields{f};
                node = subNode.(fld);

                % Case 1: this is a behavioral node (Stim, Rest, etc.)
                if isstruct(node) && isfield(node, 'data')
                    totalNodes = totalNodes + 1;

                    if isfield(node, 'NormData') && ~isempty(node.NormData)
                        normNodes = normNodes + 1;
                    else
                        missingNodes{end+1,1} = sprintf('%s.%s.%s', dataType, subName, fld); %#ok<AGROW>
                    end

                % Case 2: direct data (no behavior layer)
                elseif strcmp(fld,'data')
                    totalNodes = totalNodes + 1;
                    if isfield(subNode,'NormData') && ~isempty(subNode.NormData)
                        normNodes = normNodes + 1;
                    else
                        missingNodes{end+1,1} = sprintf('%s.%s (direct)', dataType, subName); %#ok<AGROW>
                    end
                end
            end
        end
    end
end

% ===================================================================
% SUMMARY REPORT
% ===================================================================
fprintf('\n-------------------------------------------------------------\n');
fprintf('  Normalization Coverage Summary\n');
fprintf('-------------------------------------------------------------\n');
fprintf('  Total fields with data:           %d\n', totalNodes);
fprintf('  Fields containing NormData:       %d\n', normNodes);
fprintf('  Coverage:                         %.2f %%\n', 100*normNodes/max(totalNodes,1));

if isempty(missingNodes)
    fprintf('\n✅ All data fields have normalized counterparts.\n');
else
    fprintf('\n⚠️  The following fields are missing NormData:\n');
    for i = 1:numel(missingNodes)
        fprintf('   • %s\n', missingNodes{i});
    end
end

fprintf('=============================================================\n\n');
end
