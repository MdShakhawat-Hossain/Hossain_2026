function MainScript_ControlComparison(mode,cfg)
% Read-only analysis of sensor and control recordings. See README.txt.
if nargin<1 || isempty(mode), mode='all'; end
if nargin<2 || isempty(cfg), cfg=ControlComparison_Config(); end
mode=validatestring(mode,{'all','figures','finalxcorr','finalstim','finalrepresentatives','finalspectral','finalminorfixes','phase2','phase2calculate','phase2figures','phase2replot','phase3','behavior','behaviorreplot','representatives','screening','spectral','spectralreplot','availability','availabilityrefresh','matched','matchedresume','matchedreplot','xcorrrevision','matchedfinal','matchedfinalresume','matchedfinalreplot'});
assertSafeOutput(cfg);
if ~isfolder(cfg.outputRoot), mkdir(cfg.outputRoot); end
switch mode
    case {'all','figures'}
        CC_ManuscriptComparison(cfg,mode);
    case 'finalxcorr'
        CC_FinalXCorr(cfg); CC_FinalXCorr(cfg,true);
        CC_CollectComparison(cfg,'xcorr');
    case 'finalstim'
        CC_Representatives(cfg,{'Stim'}); CC_CollectComparison(cfg,'stim');
    case 'finalrepresentatives'
        CC_Representatives(cfg); CC_CollectComparison(cfg,'representatives');
    case 'finalspectral'
        spectralOnly(cfg);
    case 'finalminorfixes'
        CC_Representatives(cfg,{'Stim'}); CC_CollectComparison(cfg,'stim');
        CC_FinalXCorr(cfg); CC_FinalXCorr(cfg,true); CC_CollectComparison(cfg,'xcorr');
        spectralOnly(cfg);
    case 'phase2'
        CC_Phase2Calculate(cfg); CC_Phase2Plot(cfg);
    case 'phase2calculate'
        CC_Phase2Calculate(cfg);
    case 'phase2figures'
        CC_Phase2Plot(cfg);
    case 'phase2replot'
        p=fullfile(cfg.outputRoot,'Phase2','PooledEventPlots','PopulationInputs.mat');
        assert(isfile(p),'Run phase2figures first to build pooled-event plot statistics.');
        q=load(p,'PooledTraceStats','BarStats','names','plotDataSignature');
        assert(isfield(q,'plotDataSignature')&&isequaln(q.plotDataSignature,CC_PlotDataSignature(cfg)), ...
            'Plot statistics are stale; run phase2figures to rebuild them.');
        CC_Phase2Panels(q.PooledTraceStats,q.BarStats,q.names,cfg.plot.sensorColors,cfg,fullfile(fileparts(p),'Figures'));
    case 'phase3'
        CC_Behavior(cfg); CC_Representatives(cfg);
    case 'behavior'
        CC_Behavior(cfg);
    case 'behaviorreplot'
        CC_Behavior(cfg,true);
    case 'matchedfinal'
        CC_FinalMatchedAnalysis(cfg,'all');
    case 'matchedfinalresume'
        CC_FinalMatchedAnalysis(cfg,'resume');
    case 'matchedfinalreplot'
        CC_FinalMatchedAnalysis(cfg,'replot');
    case 'matched'
        CC_MatchedAnalysis(cfg,'all');
    case 'matchedresume'
        CC_MatchedAnalysis(cfg,'resume');
    case 'xcorrrevision'
        CC_MatchedXCorrRevision(cfg);
    case 'matchedreplot'
        CC_MatchedAnalysis(cfg,'replot');
    case 'availabilityrefresh'
        CC_RefreshAvailability(cfg);
    case 'availability'
        CC_SegmentAvailability(cfg);
    case 'spectral'
        CC_Spectral(cfg,'all');
    case 'spectralreplot'
        CC_Spectral(cfg,'replot');
    case 'screening'
        CC_DailyScreening(cfg);
    case 'representatives'
        CC_Representatives(cfg);
end
fprintf('\nControl comparison %s finished. Output: %s\n',mode,cfg.outputRoot);
end
function assertSafeOutput(cfg)
% Canonical paths prevent accidental writes under an input root (including ..).
out=char(java.io.File(cfg.outputRoot).getCanonicalPath());
for k=1:numel(cfg.cohorts)
    src=char(java.io.File(cfg.cohorts(k).root).getCanonicalPath());
    assert(~strcmpi(out,src) && ~startsWith(lower([out filesep]),lower([src filesep])), ...
        'Output directory must be outside every source root: %s',out);
end
end

function spectralOnly(cfg)
out=fullfile(cfg.outputRoot,'Phase4','Matched60s_Final');
Q=load(fullfile(out,'MatchedResults.mat'),'A','Sens','V','names','conds','M');
assert(isequaln(Q.M,cfg.matched),'Matched settings changed; use matchedfinal.');
CC_FinalMatchedPlots(Q.A,Q.Sens,Q.V,Q.names,Q.conds,cfg,out);
CC_CollectComparison(cfg,'spectral');
end
