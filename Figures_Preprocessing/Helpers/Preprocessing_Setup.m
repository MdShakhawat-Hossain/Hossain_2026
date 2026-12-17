function [O,out,done]=Preprocessing_Setup(O,k)
if isempty(O), O=Preprocessing_Config(); end
addpath(fileparts(mfilename('fullpath')),'-begin');
O.mode=lower(char(O.mode)); assert(ismember(O.mode,{'auto','raw','cached','figures'}),'Unknown mode');
assert(~strcmpi(O.outputRoot,O.legacyRoot),'New output root must differ from legacy root');
for r={O.gfpRoot,O.camRoot,O.autoRoot}
 assert(~strcmpi(O.outputRoot,r{1}) && ~startsWith(lower(O.outputRoot),lower([r{1} filesep])),'Output must be outside source data');
end
out=fullfile(O.outputRoot,O.folders{k}); if ~isfolder(out),mkdir(out);end
figs=fullfile(out,'Figures'); if ~isfolder(figs),mkdir(figs);end
done=strcmp(O.mode,'figures');
if done
 d=dir(fullfile(figs,'*.fig')); assert(~isempty(d),'No saved final FIG files in %s; run auto or cached first',figs);
 for j=1:numel(d)
  f=openfig(fullfile(d(j).folder,d(j).name),'new','visible');
  [~,nm]=fileparts(d(j).name); Preprocessing_SaveFigure(f,fullfile(figs,nm));
 end
end
end
