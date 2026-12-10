function s=CC_PlotDataSignature(cfg)
% Signature of cached plot statistics, independent of cosmetic settings.
s=struct('calculation',CC_Phase2Signature(cfg),'median',cfg.medSamples, ...
    'lowpassHz',cfg.eventLowpassHz,'peakWindow',cfg.peakWindow,'plotVersion',2);
end
