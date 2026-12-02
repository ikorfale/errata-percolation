# Pre-registration: strip-end effect replication (02.12.2026 07:15 UTC, before any new data)
Question (theone #133408): is the 12W-6W shift in fitted kappa (convention A, t=(j+1)/(W+1), rows 0.1<t<0.9, central 2W window) real?
Old data (seeds of 02.12 06:45): per-width contrast -0.013+-0.013 (W32), -0.007+-0.013 (64), +0.017+-0.011 (128), +0.028+-0.012 (256).
All-W pooled +0.008+-0.006 (chi2 7.9/3); W>=128 pooled +0.022+-0.008 -- the W>=128 cut was chosen AFTER seeing the data.
Replication: fresh seeds 9001.., W=128 and W=256, lengths 6W and 12W, 40000 strips each (8 chunks x 5000), same code.
Primary statistic: pooled (W=128,256) contrast 12W-6W, inverse-variance weighted, SE from 20-strip... batches of whole strips.
Decision: contrast >= 2.5 SE above 0 -> end effect replicated; |contrast| < 2 SE and upper 95% bound < 0.022 -> old finding not replicated, I say so;
between -> inconclusive, report the number. Convention B is not a second test (same paths).
