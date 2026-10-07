#!/usr/bin/env python3
"""Manuscript Table 3 (Sect. 3.4): sensitivity of the Acero et al. (2011) basin event-frequency
trend and seasonal significance to the rain-day definition (DR > 0 as in Acero et al.; >= 1.0 mm),
the reference percentile that fixes the number of exceedances (95th, 99th) and the basin-coverage
criterion (5, 10, 20%). Ferro-Segers declustering throughout. Writes results/Table3_sensitivity.csv."""
import os, numpy as np, pandas as pd
from acero_core import *

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
D = load(); V = D["V"]; years = D["years"]; year, sy, sidx = D["year"], D["sy"], D["sidx"]
rows = []


def ann_count(days): return np.array([(year[days] == y).sum() for y in years])
def seas_count(days, k): return np.array([((sy[days] == y) & (sidx[days] == k)).sum() for y in years])


for wet in [0.0, 1.0]:
    for pct in [95.0, 99.0]:
        A = acero_threshold(D, wet=wet, ref_pct=pct)
        frac = (V > A["u"]).sum(1) / D["ncell"]
        for cov in [0.05, 0.10, 0.20]:
            evd = np.where(frac >= cov)[0]
            theta, r, cl, pk = ferro_segers_decluster(evd, frac[evd]); peak = evd[pk]
            ann = ann_count(peak)
            m = mk_test(ann, years)
            sig = [S for k, S in enumerate(SEASONS) if mk_test(seas_count(peak, k), years)["p"] < 0.05]
            rows.append(dict(rain_day="> 0 mm" if wet == 0 else f">= {wet} mm", ref_pct=int(pct),
                             coverage_pct=int(cov * 100), mean_events_yr=round(ann.mean(), 2),
                             sen_per_decade=round(m["slope"] * 10, 2), p=m["p"], significant=m["p"] < 0.05,
                             sig_seasons=", ".join(sig) or "(none)"))
            print(rows[-1])
pd.DataFrame(rows).to_csv(f"{OUT}/Table3_sensitivity.csv", index=False)
