function Audit = MainScript_SignalProcessing(mode,cfg)
% Read-only figure pipeline; no dependency on ControlComparison.
if nargin<1 || isempty(mode), mode='gfpscreening'; end
if nargin<2 || isempty(cfg), cfg=SignalProcessing_Config(); end
switch lower(char(mode))
    case 'gfpscreening'
        Audit=SP_GFPScreening(cfg);
    otherwise
        error('Unknown mode: %s. Available: gfpscreening.',char(mode));
end
end
