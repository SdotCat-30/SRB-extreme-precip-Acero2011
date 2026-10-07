#!/usr/bin/env python3
"""Core routines for the Salt River Basin (SRB) extreme-rainfall analysis following
Acero, F. J., J. A. Garcia, and M. C. Gallego, 2011: Peaks-over-threshold study of trends in
extreme rainfall over the Iberian Peninsula. J. Climate, 24, 1089-1105, doi:10.1175/2010JCLI3627.1

Manuscript Sect. 2.1, for each PRISM grid cell and each season s:
  u_s(t) = m_s(t) + alpha_s
  m_s(t) = a + b t      linear regression of the seasonal mean rainfall per rain day on year;
                        u_s(t) is constant within a season-year
  alpha_s               percentile of {DR(t) - m_s(t) | DR(t) > m_s(t)} chosen so that the number of
                        exceedances of u_s(t) equals the number of exceedances of the 95th
                        percentile of rain-day precipitation in that season
Sect. 2.2: Ferro & Segers (2003) automatic (intervals) declustering.
Sect. 2.3: Mann-Kendall test and Sen slope with 95% confidence interval.
"""
import os
import numpy as np, pandas as pd, xarray as xr
from scipy.stats import norm

# data paths: repository root by default, override with SRB_PRCP_NC / SRB_WATERSHED
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NC = os.environ.get("SRB_PRCP_NC", os.path.join(ROOT, "PRCP_clipped_watershed.nc"))
WATERSHED = os.environ.get("SRB_WATERSHED", os.path.join(ROOT, "watershed.gpkg"))
SEASONS = ["DJF", "MAM", "JJA", "SON"]
MONTH2SEAS = {12: 0, 1: 0, 2: 0, 3: 1, 4: 1, 5: 1, 6: 2, 7: 2, 8: 2, 9: 3, 10: 3, 11: 3}


# ----------------------------------------------------------------------------- data
def load(nc=NC):
    ds = xr.open_dataset(nc)
    v = ds["data"].values.astype("float64")                 # (time, lat, lon)
    t = pd.to_datetime(ds.time.values)
    cellmask = np.isfinite(v[0])
    D = dict(v=v, V=v[:, cellmask],                        # V: (time, ncell)
             lat=ds.lat.values, lon=ds.lon.values, cellmask=cellmask,
             time=t, year=t.year.values, month=t.month.values, doy=t.dayofyear.values)
    D["sidx"] = np.array([MONTH2SEAS[m] for m in D["month"]])
    # season-year: December belongs to the following year's winter (DJF)
    D["sy"] = D["year"] + (D["month"] == 12)
    D["years"] = np.arange(D["year"].min(), D["year"].max() + 1)
    D["ncell"] = int(cellmask.sum())
    return D


def to_grid(vals, cellmask):
    g = np.full(cellmask.shape, np.nan); g[cellmask] = vals; return g


def is_rain(x, wet):
    """Rain day: DR >= wet (mm); wet == 0 means DR > 0 as in Acero et al. (2011)."""
    return x > 0 if wet == 0 else x >= wet


# ------------------------------------------------------------------- thresholds
def acero_threshold(D, wet=1.0, ref_pct=95.0, fit_years=None):
    """Acero et al. (2011) time-varying threshold u_s(t) = m_s(t) + alpha_s, per cell & season.

    Returns dict with
      u      (time, ncell) threshold for every day
      a, b   (4, ncell)    regression intercept (at t=0 CE) and slope (mm / yr) of m_s(t)
      alpha  (4, ncell)    alpha_s (mm)
      alpha_pct (4,ncell)  percentile level of alpha_s within the departures above m_s(t)
      mbar   (4, nyear, ncell) seasonal mean rainfall per rain day (the regression data)
      n95    (4, ncell)    reference number of exceedances (95th pct of rain days)
      nexc   (4, ncell)    realised number of exceedances of u_s(t)
    The regression is fitted to season-years in `fit_years` (default: 1981..2024); the partial
    DJF 2025 (December 2024 only) uses the fitted line, i.e. no separate data point.
    """
    V, sidx, sy = D["V"], D["sidx"], D["sy"]
    years = D["years"] if fit_years is None else fit_years
    T, NCL = V.shape
    u = np.full((T, NCL), np.nan)
    out = {k: np.full((4, NCL), np.nan) for k in ["a", "b", "alpha", "alpha_pct", "n95", "nexc", "q95"]}
    mbar = np.full((4, len(years), NCL), np.nan)
    for s in range(4):
        ds_ = sidx == s
        Vs, sys_ = V[ds_], sy[ds_]
        rain = is_rain(Vs, wet)
        # seasonal mean rainfall per rain event, per season-year
        for iy, y in enumerate(years):
            sel = sys_ == y
            r = rain[sel]; x = np.where(r, Vs[sel], np.nan)
            with np.errstate(invalid="ignore"):
                mbar[s, iy] = np.where(r.sum(0) > 0, np.nanmean(x, axis=0), np.nan)
        for c in range(NCL):
            mb = mbar[s, :, c]; ok = np.isfinite(mb)
            b, a = np.polyfit(years[ok].astype(float), mb[ok], 1)
            m_day = a + b * sys_.astype(float)
            x = Vs[:, c]
            q95 = np.percentile(x[rain[:, c]], ref_pct)
            n95 = int((x > q95).sum())
            dep = x - m_day
            dep_pos = np.sort(dep[dep > 0])[::-1]
            alpha = dep_pos[n95] if n95 < len(dep_pos) else 0.0
            u_c = m_day + alpha
            u[ds_, c] = u_c
            out["a"][s, c], out["b"][s, c], out["alpha"][s, c] = a, b, alpha
            out["alpha_pct"][s, c] = 100.0 * (1 - n95 / len(dep_pos))
            out["n95"][s, c], out["q95"][s, c] = n95, q95
            out["nexc"][s, c] = int((x > u_c).sum())
    out.update(u=u, mbar=mbar, fit_years=years, wet=wet, ref_pct=ref_pct)
    return out


# ---------------------------------------------------------------- declustering
def ferro_segers_theta(idx):
    """Intervals estimator of the extremal index (Ferro & Segers 2003; Acero et al. 2011 Eq. 1)."""
    idx = np.asarray(idx)
    N = len(idx)
    if N < 3: return 1.0
    Ti = np.diff(idx).astype(float)
    if Ti.max() <= 2:
        th = 2 * Ti.sum() ** 2 / ((N - 1) * np.sum(Ti ** 2))
    else:
        den = (N - 1) * np.sum((Ti - 1) * (Ti - 2))
        th = 2 * np.sum(Ti - 1) ** 2 / den if den > 0 else 1.0
    return float(min(1.0, th))


def ferro_segers_decluster(idx, values=None):
    """Automatic runs declustering with run length T_(C) estimated from the data
    (Ferro & Segers 2003): the C-1 largest inter-exceedance times, C = nint(theta*N),
    are inter-cluster times (ties -> fewer clusters). Returns theta, run length (days),
    list of clusters (arrays of positions into idx) and the peak position of each cluster
    (argmax of `values`, or the first member if values is None)."""
    idx = np.asarray(idx); N = len(idx)
    if N == 0: return 1.0, 0, [], np.array([], int)
    if N == 1: return 1.0, 0, [np.array([0])], np.array([0])
    theta = ferro_segers_theta(idx)
    Ti = np.diff(idx)
    C = int(min(max(1, np.rint(theta * N)), N))
    sTi = np.sort(Ti)[::-1]
    r = int(sTi[C - 1]) if C - 1 < len(sTi) else 0          # T_(C)
    cut = np.where(Ti > r)[0]                                # boundaries after these positions
    starts = np.r_[0, cut + 1]; ends = np.r_[cut + 1, N]
    clusters = [np.arange(a, b) for a, b in zip(starts, ends)]
    if values is None:
        peaks = starts.copy()
    else:
        values = np.asarray(values)
        peaks = np.array([cl[np.argmax(values[cl])] for cl in clusters])
    return theta, r, clusters, peaks


# ----------------------------------------------------------------------- trends
def mk_test(x, t=None):
    """Mann-Kendall (tie-corrected) on the finite values; Sen slope uses actual time spacing.
    Returns dict(z, p, slope, lo, hi, n, var_s, s)."""
    x = np.asarray(x, float)
    t = np.arange(len(x), dtype=float) if t is None else np.asarray(t, float)
    ok = np.isfinite(x); x, t = x[ok], t[ok]; n = len(x)
    if n < 4:
        return dict(z=np.nan, p=np.nan, slope=np.nan, lo=np.nan, hi=np.nan, n=n, var_s=np.nan, s=np.nan)
    s = 0.0
    for i in range(n - 1): s += np.sum(np.sign(x[i + 1:] - x[i]))
    _, c = np.unique(x, return_counts=True)
    var = (n * (n - 1) * (2 * n + 5) - np.sum(c * (c - 1) * (2 * c + 5))) / 18.0
    z = (s - np.sign(s)) / np.sqrt(var) if (s != 0 and var > 0) else 0.0
    p = 2 * (1 - norm.cdf(abs(z)))
    ii, jj = np.triu_indices(n, 1)
    sl = np.sort((x[jj] - x[ii]) / (t[jj] - t[ii]))
    M = len(sl); Ca = 1.96 * np.sqrt(var)
    lo = sl[max(0, min(int(np.floor((M - Ca) / 2)), M - 1))]
    hi = sl[max(0, min(int(np.ceil((M + Ca) / 2)) - 1, M - 1))]
    return dict(z=z, p=p, slope=np.median(sl), lo=lo, hi=hi, n=n, var_s=var, s=s)
