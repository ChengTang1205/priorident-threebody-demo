function cfg = three_body_config()
%THREE_BODY_CONFIG Parameters shared by all four identification methods.
cfg.seed = 260804;
cfg.trimTau = 0.30;
cfg.rrTolerance = 1e-3;
cfg.rrLookAhead = 3;
cfg.maxSparsity = 20;
cfg.configNames = ["no-prior/strong", "no-prior/weak", ...
    "prior/strong", "PriorIDENT"];
end
