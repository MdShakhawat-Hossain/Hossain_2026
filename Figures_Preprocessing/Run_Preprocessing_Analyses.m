function Run_Preprocessing_Analyses(mode,selection)
% Run all six or a selected subset; candidate searches are intentionally separate.
O=Preprocessing_Config(); if nargin>=1 && ~isempty(mode),O.mode=mode;end
if nargin>=2 && ~isempty(selection),O.run=selection;end
assert(all(ismember(O.run,1:6)),'Analysis IDs must be 1..6');
F={@MainScript_PhotobleachingCorrection,@MainScript_HemodynamicCorrection,@MainScript_GFP_FourModels,@MainScript_CaMKIIa_FourModels,@MainScript_Normalization_Comparison,@MainScript_ClockSynchronization};
failed={};
for k=O.run(:)'
 fprintf('\n=== %d. %s (%s) ===\n',k,O.folders{k},O.mode);
 try,F{k}(O);catch ME,warning('%s: %s',O.folders{k},ME.message);failed(end+1,:)={O.folders{k},ME.message};end %#ok<AGROW>
end
if ~isempty(failed),disp(failed);error('One or more analyses failed; see messages above.');end
fprintf('\nCompleted requested analyses: %s\n',O.outputRoot);
end
