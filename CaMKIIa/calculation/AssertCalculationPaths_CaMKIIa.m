function AssertCalculationPaths_CaMKIIa(sourceDir,outputDir)
% PURPOSE
% Validate that the input data folder exists and prevent analysis output
% from being written into the source CombinedImaging folder.
%
% sourceDir  = animal-specific CombinedImaging folder
% outputDir  = analysis/results folder

src = char(java.io.File(sourceDir).getCanonicalPath());
out = char(java.io.File(outputDir).getCanonicalPath());

%% Source must exist
assert(isfolder(src), ...
    'CaMKIIa:MissingSource', ...
    'Source directory does not exist: %s', src);

%% Output must exist
assert(isfolder(out), ...
    'CaMKIIa:MissingOutput', ...
    'Output directory does not exist: %s', out);

%% Do not write directly into CombinedImaging
assert(~strcmpi(src,out), ...
    'CaMKIIa:OutputBoundary', ...
    'Output directory cannot be the same as the source CombinedImaging directory.');

%% Do not write into any subfolder of CombinedImaging
assert(~startsWith(lower(out),lower([src filesep])), ...
    'CaMKIIa:OutputBoundary', ...
    'Output directory cannot be inside the source CombinedImaging directory.');

end