function s=CC_Phase2Signature(cfg)
s=struct('version',cfg.phase2Version,'cohorts',cfg.cohorts,'selection',cfg.GFPSelection,'epoch',cfg.eventEpoch,'baseline',cfg.eventBaseline,'bounds',cfg.whiskBounds);
end
