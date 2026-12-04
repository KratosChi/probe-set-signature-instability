"""Subsample-level bootstrap for the mean Kuncheva index (editor comment 27).

The 435 pairwise index values from 30 subsamples are not independent: each
subsample contributes to 29 pairs. Resampling pairs would therefore understate
the uncertainty. Here the resampling unit is the SUBSAMPLE: 30 subsamples are
drawn with replacement, the mean Kuncheva index is recomputed over all pairs of
distinct draws, and the procedure is repeated 2,000 times. Percentile intervals
are reported.
"""
import json, itertools, numpy as np

P = 22215
KS = [10, 25, 50, 100]
B = 2000
rng = np.random.default_rng(20260827)

out = {}
for tag, f, name in [('A', 'selections_A.json', 'GSE28497'),
                     ('B', 'selections_B.json', 'GSE71935')]:
    sel = json.load(open(f))[tag]['selections']
    out[name] = {}
    for m, runs in sel.items():
        n = len(runs)
        out[name][m] = {}
        for k in KS:
            sets = [set(r[:k]) for r in runs]
            # full pairwise overlap matrix
            R = np.zeros((n, n))
            for i, j in itertools.combinations(range(n), 2):
                R[i, j] = R[j, i] = len(sets[i] & sets[j])
            chance = k * k / P
            I = (R - chance) / (k - chance)
            iu = np.triu_indices(n, 1)
            point = float(I[iu].mean())
            sd = float(I[iu].std(ddof=1))
            boots = np.empty(B)
            for b in range(B):
                idx = rng.integers(0, n, n)
                vals = [I[a, c] for a, c in itertools.combinations(idx, 2) if a != c]
                boots[b] = np.mean(vals)
            lo, hi = np.percentile(boots, [2.5, 97.5])
            out[name][m][k] = {'mean': round(point, 4),
                               'sd_pairs': round(sd, 4),
                               'ci_lo': round(float(lo), 4),
                               'ci_hi': round(float(hi), 4),
                               'se_boot': round(float(boots.std(ddof=1)), 4)}
            print(f"{name:9s} {m:8s} k={k:3d}  {point:.3f}  SD(pairs) {sd:.3f}"
                  f"  95% CI {lo:.3f}-{hi:.3f}  (half-width {(hi-lo)/2:.3f})")

json.dump(out, open('results_boot_stability.json', 'w'), indent=1)
print("\nwrote results_boot_stability.json")
